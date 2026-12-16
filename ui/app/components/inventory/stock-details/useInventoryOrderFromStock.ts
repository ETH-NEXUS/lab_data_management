import { ref } from 'vue'
import { useQueryClient } from '@tanstack/vue-query'
import { useInventoryOrderStore } from '~/stores/inventory/InventoryOrderStore'
import { type CreateInventoryOrderPayload, INVENTORY_ORDERS_QUERY_KEY } from '~/types/inventory'
import { getErrorMessage } from '~/utils/errors'

/**
 * Ordering a material straight from a stock item ("Order" button):
 * opens the order window, saves the order, and shows a notification with a link to it.
 *
 * The order window itself (InventoryOrderCreateModal) builds the payload; this only saves it.
 */
export const useInventoryOrderFromStock = () => {
  const { t } = useI18n()
  const toast = useToast()
  const queryClient = useQueryClient()
  const inventoryOrderStore = useInventoryOrderStore()

  const isOrderModalOpen = ref(false)

  const openOrderModal = (): void => {
    isOrderModalOpen.value = true
  }

  const openCreatedOrder = (orderId: number): void => {
    void navigateTo({
      path: '/inventory/orders',
      query: {
        order: String(orderId),
      },
    })
  }

  /**
   * Saves the order and refreshes the order list, which also refreshes
   * the order history shown in the stock details.
   *
   * Accepted payload example:
   * - `{ material_id: 12, order_unit_id: 8, amount: '2', order_date: '2026-12-14T00:00:00Z', status: 'tentative', notes: null }`
   */
  const saveOrder = async (payload: CreateInventoryOrderPayload): Promise<void> => {
    try {
      const createdOrder = await inventoryOrderStore.createOrder(payload)
      // Closed before the order list is loaded again, so the window does not wait for that request.
      isOrderModalOpen.value = false
      await queryClient.invalidateQueries({ queryKey: INVENTORY_ORDERS_QUERY_KEY })

      const isOnOrderList = createdOrder.status === 'tentative'
      toast.add({
        title: isOnOrderList
          ? t('inventory.stock_drawer.order.added_to_order_list')
          : t('inventory.stock_drawer.order.order_registered'),
        color: 'success',
        // Longer than the usual 2.5 s, so there is time to click the link.
        duration: 8000,
        actions: [
          {
            label: t('inventory.stock_drawer.order.open_order', { orderId: createdOrder.id }),
            color: 'neutral',
            variant: 'outline',
            onClick: () => openCreatedOrder(createdOrder.id),
          },
        ],
      })
    } catch (err: unknown) {
      toast.add({
        title: t('inventory.stock_drawer.order.save_failed'),
        description: getErrorMessage(err),
        color: 'error',
        duration: 4000,
      })
    }
  }

  return {
    isOrderModalOpen,
    openOrderModal,
    saveOrder,
  }
}
